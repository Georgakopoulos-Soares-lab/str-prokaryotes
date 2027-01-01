"""Permutation test: do the insertions carry known transposon ends more often than shuffled ends?

Usage: python permutation_test.py LOCI.pkl ISFINDER_FOLDER OUTPUT_FOLDER [number of permutations] [seed]
LOCI.pkl: one row per gene with the locus sequence (seq), gene start and end in it (a, b), family (fam2), assembly (asm).
ISFINDER_FOLDER: IS.fna and IS.csv (ISfinder sequences and annotations).

A match needs both 14-base ends of one ISfinder element, inverted, within 600 bases of the gene (at most 4 mismatches
in the 28 bases), and an exact direct repeat of at least 5 bases beside them whose length is within 1 base of the
length listed for that element, or of the family median where none is listed. In each permutation one random order
of the 14 positions is applied to every end of every element, so base composition and similarity among ends are kept.
"""
import sys, os, re, ctypes, subprocess, tempfile, time
import numpy as np, pandas as pd
from multiprocessing import Pool

C_CODE = r"""
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#define K 14
#define HB 24
static inline int dist(uint32_t a,uint32_t b){uint32_t x=a^b; x=(x|(x>>1))&0x5555555; return __builtin_popcount(x);}
static inline uint32_t hs(uint32_t v){return (v*2654435769u)>>(32-HB);}
/* a pair of ends with at most 4 mismatches in total has one end with at most 2: index all such neighbours of every end,
   then score each candidate locus x element pair in full (best position of each end, either orientation) */
int scan(const uint8_t*s,const int64_t*off,int nl,const int32_t*L0,const int32_t*L1,const int32_t*R0,const int32_t*R1,
         const uint32_t*tl,const uint32_t*tr,int nt,int lim,int32_t*out,int maxout){
 size_t cap=(size_t)nt*2*862+8, ne=0; int32_t*head=malloc(sizeof(int32_t)<<HB),*next=malloc(4*cap),*tip=malloc(4*cap); uint32_t*key=malloc(4*cap);
 memset(head,255,sizeof(int32_t)<<HB);
 #define ADD(v,t) {uint32_t h_=hs(v); key[ne]=v; tip[ne]=t; next[ne]=head[h_]; head[h_]=ne++;}
 for(int t=0;t<nt;t++) for(int e=0;e<2;e++){uint32_t w=e?tr[t]:tl[t]; ADD(w,t)
   for(int i=0;i<K;i++) for(uint32_t x=1;x<4;x++){uint32_t w1=w^(x<<(2*i)); ADD(w1,t)
     for(int j=i+1;j<K;j++) for(uint32_t y=1;y<4;y++){uint32_t w2=w1^(y<<(2*j)); ADD(w2,t)}}}
 int no=0; int32_t*seen=malloc(4*nt); memset(seen,255,4*nt);
 static uint32_t fw[8000],rv[8000]; static int pf[8000],pr[8000];
 for(int g=0;g<nl;g++){const uint8_t*q=s+off[g]; int nf=0,nr=0;
  for(int i=L0[g];i+K<=L1[g];i++){uint32_t v=0;int ok=1;for(int j=0;j<K;j++){if(q[i+j]>3){ok=0;break;}v=(v<<2)|q[i+j];} if(ok){fw[nf]=v;pf[nf++]=i;}}
  for(int i=R0[g];i+K<=R1[g];i++){uint32_t v=0;int ok=1;for(int j=0;j<K;j++){if(q[i+K-1-j]>3){ok=0;break;}v=(v<<2)|(3-q[i+K-1-j]);} if(ok){rv[nr]=v;pr[nr++]=i+K;}}
  for(int z=0;z<nf+nr;z++){uint32_t v=z<nf?fw[z]:rv[z-nf];
   for(int32_t c=head[hs(v)];c>=0;c=next[c]) if(key[c]==v&&seen[tip[c]]!=g){int t=tip[c]; seen[t]=g;
    int a1=99,a2=99,b1=99,b2=99,p1=0,p2=0,r1=0,r2=0;
    for(int i=0;i<nf;i++){int d=dist(fw[i],tl[t]); if(d<a1){a1=d;p1=pf[i];} d=dist(fw[i],tr[t]); if(d<a2){a2=d;p2=pf[i];}}
    for(int i=0;i<nr;i++){int d=dist(rv[i],tr[t]); if(d<b1){b1=d;r1=pr[i];} d=dist(rv[i],tl[t]); if(d<b2){b2=d;r2=pr[i];}}
    int S=a1+b1,x=p1,y=r1; if(a2+b2<S){S=a2+b2;x=p2;y=r2;}
    if(S<=lim){ if(no>=maxout) return -1; int32_t*o=out+5*no++; o[0]=g;o[1]=t;o[2]=S;o[3]=x;o[4]=y; }
   }}
 }
 free(head);free(next);free(tip);free(key);free(seen); return no;
}
"""
CODE = np.full(256, 4, np.uint8)
for i, c in enumerate(b'ACGT'): CODE[c] = i
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
def pack(t):
    v = 0
    for c in t: v = v << 2 | 'ACGT'.index(c)
    return v

def ends_table(folder):
    ann = pd.read_csv(folder + '/IS.csv').drop_duplicates('Name').set_index('Name'); seq = {}
    for x in open(folder + '/IS.fna').read().split('>')[1:]:
        h, s = x.split('\n', 1); seq[h.split()[0]] = s.replace('\n', '').upper()
    rows = []
    for h, s in seq.items():
        name = h.split('_')[0]
        l, r = s[:14], rc(s[-14:])
        rows.append((name, h.split('_')[1] if '_' in h else '', l, r, sum(p == q for p, q in zip(l, r)), ann.DR.get(name)))
    T = pd.DataFrame(rows, columns='name fam l r im dr'.split())
    T = T[(T.im >= 9) & T.l.str.fullmatch('[ACGT]+') & T.r.str.fullmatch('[ACGT]+')].reset_index(drop=True)
    d = pd.to_numeric(T.dr.astype(str).str.extract(r'(\d+)')[0], errors='coerce')
    T['repeat'] = d.fillna(T.fam.map(d.groupby(T.fam).median())); return T

def setup(loci, folder, lib):
    global Z, T, A, ts
    Z, T = loci, ends_table(folder); ts = ctypes.CDLL(lib)
    e = [CODE[np.frombuffer(s.encode(), np.uint8)] for s in Z.seq]; n = np.array([len(x) for x in e])
    a, b = Z.a.to_numpy(int), Z.b.to_numpy(int)
    A = (np.concatenate(e), np.r_[0, np.cumsum(n)].astype(np.int64), len(e), *(v.astype(np.int32) for v in
         (np.maximum(0, a - 600), a + 3, b - 3, np.minimum(n, b + 600))))

def repeat_length(s, x, y): return max((n for n in range(4, 14) if x >= n and s[x-n:x] == s[y:y+n]), default=0)

def count(order, detail=False):
    p = lambda v: v.ctypes.data_as(ctypes.c_void_p); f = lambda s: pack([s[i] for i in order])
    tl, tr = (np.array([f(s) for s in T[c]], np.uint32) for c in 'lr'); out = np.zeros((2000000, 5), np.int32)
    k = ts.scan(p(A[0]), p(A[1]), A[2], *(p(v) for v in A[3:]), p(tl), p(tr), len(T), 4, p(out), len(out)); assert k >= 0
    rep = T['repeat'].to_numpy(); hit = []
    for g, t, d, x, y in out[:k].tolist():
        n = repeat_length(Z.seq.iloc[g], x, y)
        if n >= 5 and abs(n - rep[t]) <= 1: hit.append((g, t, d, x, y, n))
    H = pd.DataFrame(hit, columns='locus end mismatches x y repeat'.split())
    if detail: return H
    return H.locus.nunique(), Z.asm.iloc[H.locus.unique()].nunique(), len(set(out[:k, 0].tolist()))

def main(loci, folder, outdir, nperm=200, seed=20261231):
    t0 = time.time(); os.makedirs(outdir, exist_ok=True); tmp = tempfile.mkdtemp()
    open(tmp + '/s.c', 'w').write(C_CODE); subprocess.run(['gcc', '-O3', '-march=native', '-shared', '-fPIC', '-o', tmp + '/s.so', tmp + '/s.c'], check=True)
    full = pd.read_pickle(loci); identity = tuple(range(14))
    r1 = np.random.default_rng(1); first_six = [identity[::-1]] + [tuple(int(i) for i in r1.permutation(14)) for _ in range(5)]
    setup(full, folder, tmp + '/s.so')   # check: the original scan, all 11,534 genes, gave 14 and 3,0,0,2,1,4
    print('check on all', len(full), 'genes: observed', count(identity)[0], 'first six', [count(o)[0] for o in first_six], flush=True)
    ins = full[full.fam2.isin(['TIGR02436', 'GxxExxY', 'DUF559'])].reset_index(drop=True); setup(ins, folder, tmp + '/s.so')
    obs = count(identity); H = count(identity, True).sort_values('mismatches').drop_duplicates('locus')
    H['family'] = ins.fam2.values[H.locus]; H['genus'] = ins.genus.values[H.locus]; H['assembly'] = ins.asm.values[H.locus]
    H['element'] = T.name.values[H.end]; H['IS_family'] = T.fam.values[H.end]
    H[['family', 'genus', 'assembly', 'element', 'IS_family', 'mismatches', 'repeat']].to_csv(outdir + '/observed_matches.csv', index=False)
    rng = np.random.default_rng(seed); orders = []; used = {identity, *first_six}
    while len(orders) < nperm:
        o = tuple(int(i) for i in rng.permutation(14))
        if o not in used: used.add(o); orders.append(o)
    with Pool(4, setup, (ins, folder, tmp + '/s.so')) as pool: res = pool.map(count, orders, chunksize=2)
    R = pd.DataFrame(res, columns=['insertions_matched', 'genomes_with_a_match', 'insertions_with_ends_only'])
    R.insert(0, 'permutation', range(1, nperm + 1)); R.insert(1, 'position_order', ['-'.join(str(i + 1) for i in o) for o in orders])
    R.to_csv(outdir + '/permutation_counts.csv', index=False); S = []
    for c, o in zip(R.columns[2:], obs):
        v = R[c]; S.append((c, len(ins), len(T), nperm, seed, o, round(v.mean(), 3), *np.percentile(v, [2.5, 50, 97.5]), v.max(), int((v >= o).sum()), round(((v >= o).sum() + 1) / (nperm + 1), 4)))
    S = pd.DataFrame(S, columns='quantity insertions elements permutations seed observed mean p2.5 median p97.5 maximum permutations_at_least_observed one_sided_p'.split())
    S.to_csv(outdir + '/permutation_summary.csv', index=False); print(S.T.to_string()); print(R.insertions_matched.value_counts().sort_index().to_dict(), round(time.time() - t0), 's')

if __name__ == '__main__':
    a = sys.argv; main(a[1], a[2], a[3], *(int(v) for v in a[4:6]))

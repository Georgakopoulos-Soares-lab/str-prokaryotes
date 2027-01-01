# unit, flanks and opposite arms of every STR locus, read from the genomes: python 3_read_units.py <tables> <work folder>
from shared import *
import gzip
from multiprocessing import Pool
H=pd.read_pickle(W+'/loci.pkl')[['gi','ri','st','ln','k','cp','where','tig','udist','ddist']]
GS=np.searchsorted(GT[:,0],np.arange(ng+1)); HG=dict(list(H.groupby('gi'))); E0=H.iloc[:0]
code=np.full(256,4,np.uint8); 
for i,c in enumerate(b'ACGT'): code[c]=i
K=20
def rc(u): return u.translate(str.maketrans('ACGT','TGCA'))[::-1]
def kmers(a):
    x=a.astype(np.int64); n=len(a)-K+1
    if n<1: return np.zeros(0,np.int64),np.zeros(0,bool)
    f=np.zeros(n,np.int64); r=np.zeros(n,np.int64); bad=np.zeros(n,bool)
    for j in range(K): w=x[j:j+n]; f=(f<<2)|(w&3); r|=((3-(w&3))<<(2*j)); bad|=w>3
    return np.minimum(f,r),~bad
def periodic(a):   # windows of K that are nearly tandem repeats of 1 to 9 bp
    n=len(a)-K+1; o=np.zeros(n,bool)
    for p in range(1,10):
        m=(a[:-p]==a[p:]).astype(int); c=np.r_[0,np.cumsum(m)]; L=K-p; o|=(c[L:L+n]-c[:n])>=.8*L
    return o
def one(gi):
    f=f'{W}/fna/{Q.index[gi]}.fna.gz'
    if not os.path.exists(f): return None
    t=gzip.open(f,'rt').read().upper().split('>')[1:]; S=[''.join(x.split('\n')[1:]) for x in t]; h=HG.get(gi,E0); g=GT[GS[gi]:GS[gi+1]]; rng=np.random.default_rng(gi)
    A=[code[np.frombuffer(s.encode(),np.uint8)] for s in S]; km=[kmers(a) for a in A]; al=np.sort(np.concatenate([k[v] for k,v in km])); 
    def flank(ri,a,b,w=100,off=5):   # largest number of other copies of a 20-mer in the flanks, without near-periodic ones
        best=0; side=[0,0]
        for q,(x,y) in enumerate(((a-off-w,a-off),(b+off,b+off+w))):
            x=max(0,x); y=min(len(A[ri]),y)
            if y-x<K: continue
            v=km[ri][0][x:y-K+1]; ok=km[ri][1][x:y-K+1]&~periodic(A[ri][x:y]); v=v[ok]
            if len(v): side[q]=int((np.searchsorted(al,v,'right')-np.searchsorted(al,v)).max())-1
        return side
    R=[]; us=[]; bad=0
    for r in h.itertuples():
        if r.ri>=len(S): bad+=1; continue
        s=S[r.ri]; tr=s[r.st:r.st+r.ln]; u=tr[:r.k]
        if len(tr)<2*r.k or tr[r.k:2*r.k]!=u or set(u)-set('ACGT'): bad+=1; continue
        # opposite arm: two or more copies of the complement of the unit within 1.5 kb on either side, not inside the tract
        x=rc(u)*3; SP=1500; up=s[max(0,r.st-SP):r.st]; dn=s[r.st+r.ln:r.st+r.ln+SP]; c=[x[i:i+2*r.k] for i in range(r.k)]
        hu=max((up.rfind(q) for q in c)); hd=min((d for d in (dn.find(q) for q in c) if d>=0),default=-1)
        same=[(u*3)[i:i+2*r.k] for i in range(r.k)]; 
        fl=flank(r.ri,r.st,r.st+r.ln); R.append([gi,r.Index,canon(u),u,len(up)-hu if hu>=0 else -1,hd,*fl]); us.append(u)
    # the same arm test with the units of other loci of the genome (chance)
    ch=[]
    if len(R)>3:
        idx=rng.permutation(len(R))
        for a,b in zip(R,[R[i] for i in np.roll(np.arange(len(R)),1+rng.integers(len(R)-1))]):
            r=h.loc[a[1]]; u=b[3]; s=S[r.ri]; 
            if canon(u)==a[2]: ch.append((-1,-1)); continue
            x=rc(u)*3; up=s[max(0,r.st-1500):r.st]; dn=s[r.st+r.ln:r.st+r.ln+1500]; c=[x[i:i+2*len(u)] for i in range(len(u))]; ch.append((int(any(q in up for q in c) or any(q in dn for q in c)),len(u)))
    # random places between genes
    C=[]
    for ri in np.unique(g[:,1]):
        q=g[g[:,1]==ri]; q=q[np.argsort(q[:,2])]; e=np.maximum.accumulate(q[:-1,3]); b=q[1:,2]; m=(b-e)>=40; C+= [(ri,x,y) for x,y in zip(e[m],b[m])]
    rn=[]
    if C:
        C=np.array(C); w=(C[:,2]-C[:,1]).astype(float); i=rng.choice(len(C),min(60,len(C)),p=w/w.sum(),replace=True)
        for ri,x,y in C[i]:
            if ri<len(A): p=int(rng.integers(x,y)); rn.append([gi,*flank(ri,p,p+25)])
    bc=np.bincount(np.concatenate(A),minlength=5)[:4]
    return gi,R,ch,rn,bad,bc/bc.sum(),sum(map(len,S))
if __name__=='__main__':
    sel=[i for i in range(ng) if os.path.exists(f'{W}/fna/{Q.index[i]}.fna.gz')]; sel=np.random.default_rng(3).permutation(sel)
    with Pool(4) as p: out=[o for o in p.imap_unordered(one,sel,chunksize=4) if o]
    pickle.dump(out,open(W+'/units.pkl','wb')); print(len(out),'genomes',sum(len(x[1]) for x in out),'loci; not read',sum(x[4] for x in out))

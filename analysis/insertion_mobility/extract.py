import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import os,sys,re,gzip,pickle,numpy as np
from multiprocessing import Pool
N=STR_WORK+'/mobility/work/.cache/ncbi'; O=STR_WORK+'/mobility/loci'; os.makedirs(O,exist_ok=True); FL=1500
tr_=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(tr_)[::-1]
B='TCAG'; CT={a+b+c:'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16*i+4*j+k] for i,a in enumerate(B) for j,b in enumerate(B) for k,c in enumerate(B)}
aa=lambda s:''.join(CT.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
w=pickle.load(open(STR_WORK+'/mobility/want.pkl','rb')); want,pl=w['want'],w['pl']
z=np.load(N+'/genes.npz',allow_pickle=True); G=z['G']; panel=z['panel']; g0=np.searchsorted(G[:,0],np.arange(len(panel)+1)); gi={str(p):i for i,p in enumerate(panel)}
KEEP={'TIGR02436','GxxExxY','DUF559a','DUF559b','IS200','Avd'}
def one(a):
    f=f'{O}/{a}.pkl'
    if os.path.exists(f): return 1
    S=[]
    for r in gzip.open(f'{STR_WORK}/mobility/fna/{a}.fna.gz','rt').read().split('>')[1:]: h,q=r.split('\n',1); S.append((h.split()[0],re.sub('[^ACGT]','N',q.replace('\n','').upper())))
    q=G[g0[gi[a]]:g0[gi[a]+1]]; n=len(q); out=[]
    for i in np.flatnonzero(np.isin(q[:,5],list(want))):
        _,r,s,e,st,p,ps=q[i]
        if r>=len(S): continue
        ctg=S[r][1]; x=ctg[s:e]; x=x if st==1 else rc(x); fam=want[p]; prot=aa(x)
        d=dict(asm=a,fam=fam,ctg=S[r][0],s=int(s),e=int(e),st=int(st),ps=int(ps),prot=prot,i=int(i))
        if fam in KEEP:
            L=q[i-1] if i>0 and q[i-1][1]==r else None; R=q[i+1] if i+1<n and q[i+1][1]==r else None
            lo=max(0,s-FL); seq=ctg[lo:e+FL]; oa,ob=s-lo,e-lo; gl=s-L[3] if L is not None else -1; gr=R[2]-e if R is not None else -1; sl=L is not None and L[4]==st; sr=R is not None and R[4]==st; pu,pd=(str(pl[L[5]]) if L is not None else ''),(str(pl[R[5]]) if R is not None else '')
            if st==0: seq=rc(seq); oa,ob=len(seq)-ob,len(seq)-oa; gl,gr,sl,sr,pu,pd=gr,gl,sr,sl,pd,pu
            d.update(seq=seq,a=int(oa),b=int(ob),gu=int(gl),gd=int(gr),su=bool(sl),sd=bool(sr),pu=pu,pd=pd)
        out.append(d)
    pickle.dump(out,open(f+'.t','wb')); os.replace(f+'.t',f); return 1
if __name__=='__main__':
    A=[f[:-7] for f in os.listdir(STR_WORK+'/mobility/fna') if f.endswith('.fna.gz')]; A=[a for a in A if a in gi and not os.path.exists(f'{O}/{a}.pkl')]
    with Pool(3) as p: r=p.map(one,A,chunksize=8)
    print(len(A),sum(r))

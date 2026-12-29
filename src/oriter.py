# origin and terminus from cumulative GC skew in 5 kb windows; repeats, genes and expected counts by relative position between them
import numpy as np
W=5000; NB=10; RCI=np.array([3,2,1,0])
def skew(M,L):
    B=M.reshape(-1,5,5)[:,:4].sum(2).astype(float); s=B[:,2]-B[:,1]; D=np.cumsum(s-s.mean()); o=int(D.argmin()); t=int(D.argmax()); n=len(s)
    ori=min((o+1)*W,L)%L; ter=min((t+1)*W,L)%L; r=((ter-ori)%L)/L; i=np.arange(n); x=np.minimum(i*W+W/2,L-1); rt=((x-ori)%L)<((ter-ori)%L); gc=B[:,1]+B[:,2]
    lead=(s[rt].sum()-s[~rt].sum())/max(gc.sum(),1); e=s/np.maximum(gc,1); se=e.std()/np.sqrt(n) if n>3 else 1; return ori,ter,r,lead,(e[rt].mean()-e[~rt].mean())/(2*se) if rt.any() and (~rt).any() else 0
def coord(x,ori,ter,L):  # relative distance from origin (0) to terminus (1) and whether the forward strand is the leading strand
    x=np.asarray(x,float); a=(x-ori)%L; R=(ter-ori)%L; rt=a<R; return np.where(rt,a/max(R,1),((ori-x)%L)/max(L-R,1)),rt
def table(M,L,ori,ter):  # dinucleotide counts per position bin, read on the leading strand
    x=np.minimum(np.arange(len(M))*W+W/2,L-1); d,rt=coord(x,ori,ter,L); b=np.minimum((d*NB).astype(int),NB-1); T=M.reshape(-1,5,5)[:,:4,:4].astype(float); T=np.where(rt[:,None,None],T,T.transpose(0,2,1)[:,::-1,::-1]); out=np.zeros((NB,4,4)); np.add.at(out,b,T); return out

# case-study analysis: tract matching between strains, gene switching, kinship and mixed models
import numpy as np,pandas as pd,pickle,collections
from scipy import stats,optimize
import cases,genecls
def tracts(N,rep,asms):  # rep: replicon table with vol,i,asm,acc -> one row per tract
    out=[]; ai={a:i for i,a in enumerate(asms)}
    for v,g in rep.groupby('vol'):
        z=np.load(f'{N}/bulk/{v}.npz'); r=z['h_rec']; o=np.argsort(r,kind='stable'); rs=r[o]; H={c:z['h_'+c] for c in('start','len','k','copies','unit','up','dn')}
        for a,acc,i in zip(g.asm,g.acc,g.i):
            q=o[np.searchsorted(rs,i):np.searchsorted(rs,i,'right')]
            if len(q): key,fl=cases.locus_key(H['k'][q],H['up'][q],H['dn'][q]); out.append(pd.DataFrame({'gi':ai[a],'acc':acc,'st':H['start'][q],'ln':H['len'][q],'k':H['k'][q],'cp':H['copies'][q],'unit':H['unit'][q],'key':key}))
    return pd.concat(out,ignore_index=True)
def useq(u,k): return ''.join('ACGT'[(int(u)>>(2*(k-1-j)))&3] for j in range(k))
def rc(s): return s[::-1].translate(str.maketrans('ACGT','TGCA'))
def canon(s): r=[x[i:]+x[:i] for x in (s,rc(s)) for i in range(len(s))]; return min(r)
def cls_(k,b): return np.where(k==1,np.where((b==1)|(b==2),1,0),np.where(np.isin(k,(2,4)),2,np.where(k==3,3,np.where(np.isin(k,(5,7,8)),4,5))))
def place(T,d):  # which gene holds each tract, or its two neighbours
    R=d['R']; regs=d['regs']; g=np.full(len(T),-1); up=np.full(len(T),-1); dn=np.full(len(T),-1); off=np.searchsorted(R[:,0],np.arange(len(regs)+1))
    for (gi,acc),q in T.groupby(['gi','acc'],sort=False).indices.items():
        ri=[r[0] for r in regs[gi]]; 
        if acc not in ri: continue
        x=np.arange(off[gi],off[gi+1]); x=x[R[x,1]==ri.index(acc)]
        if not len(x): continue
        x=x[np.argsort(R[x,2],kind='stable')]; s,e=R[x,2],R[x,3]; st=T.st.values[q]; en=st+T.ln.values[q]; j=np.searchsorted(s,st,'right')-1
        for t in (0,1,2):
            jj=j-t; ok=(jj>=0)&(g[q]<0); w=np.where(jj>=0,jj,0); ok&=(e[w]>=en); g[q[ok]]=x[w[ok]]
        up[q]=np.where(j>=0,x[np.maximum(j,0)],-1); dn[q]=np.where(j+1<len(x),x[np.minimum(j+1,len(x)-1)],-1)
    return g,up,dn
def kin(d,minf=.95):
    R=d['R']; n=len(d['asms']); m=R[:,5]>=0; C=np.zeros((n,d['nclu']),np.int16); np.add.at(C,(R[m,0],R[m,5]),1); P=C>0; core=np.flatnonzero(((C==1).mean(0)>=minf)); ix=-np.ones(d['nclu'],int); ix[core]=np.arange(len(core)); A=np.full((n,len(core)),-1,np.int32); w=m&(ix[np.maximum(R[:,5],0)]>=0); A[R[w,0],ix[R[w,5]]]=d['pid'][w]
    S=np.zeros((n,n)); 
    for i in range(n): ok=(A[i]>=0)&(A>=0); S[i]=((A==A[i])&ok).sum(1)/np.maximum(ok.sum(1),1)
    return P,C,core,S
def center(S): J=np.eye(len(S))-1/len(S); K=J@S@J; return K/(np.trace(K)/(len(S)-1))
def lmm(y,X,G,K):  # y on each column of G with covariates X and kinship K; variance ratio fixed at its value without G
    n=len(y); w,U=np.linalg.eigh(K); w=np.maximum(w,0); Y=U.T@y; Xr=U.T@X
    def nll(h):
        v=h*w+(1-h); XV=Xr/v[:,None]; A=Xr.T@XV; b=np.linalg.solve(A,XV.T@Y); r=Y-Xr@b; return .5*(np.log(v).sum()+np.linalg.slogdet(A)[1]+(n-X.shape[1])*np.log((r**2/v).sum()))
    hs=np.r_[0,np.linspace(.02,.99,40)]; h=hs[np.argmin([nll(x) for x in hs])]; sv=1/np.sqrt(h*w+(1-h)); q,_=np.linalg.qr(Xr*sv[:,None]); ys=Y*sv; ys=ys-q@(q.T@ys)
    Gs=(U.T@G)*sv[:,None]; Gs=Gs-q@(q.T@Gs); xx=(Gs**2).sum(0); b=Gs.T@ys/np.maximum(xx,1e-12); df=n-X.shape[1]-1; rs=(ys**2).sum()-b**2*xx; se=np.sqrt(np.maximum(rs,1e-12)/df/np.maximum(xx,1e-12)); return b,se,2*stats.t.sf(abs(b/se),df),h

from scipy.cluster import hierarchy as hc
from scipy.spatial.distance import squareform
def tree(S): D=1-(S+S.T)/2; np.fill_diagonal(D,0); return hc.linkage(squareform(np.maximum(D,0),checks=False),'average')
def changes(Z,G):  # Fitch parsimony: smallest number of gains and losses for each column of a 0/1 matrix
    n=len(G); A=np.zeros((2*n-1,G.shape[1]),np.uint8); A[:n]=np.where(G>0,2,1); c=np.zeros(G.shape[1],int)
    for i,(a,b) in enumerate(Z[:,:2].astype(int)): x=A[a]&A[b]; e=x==0; c+=e; A[n+i]=np.where(e,A[a]|A[b],x)
    return c
def rint(y): r=stats.rankdata(y); return stats.norm.ppf((r-.5)/len(y))
